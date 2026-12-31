#!/usr/bin/env python3
"""Legacy multi-seed, multi-L production campaign for PC-004967 (originally run
with kmode=ob_sample for scalar models, plus the exact continuum-q tensorial
S7_tens_unif and S7_tens_gE0c series).

Note: All primary scalar results in the revised submission use the corrected
Ozawa & Biroli (PRL 2023) Appendix B four-site-averaged kernel (kmode=ob_avg)
and are reproduced by run_equilibrated.py.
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


def get_jobs(batch):
    jobs = []

    def add(series, L, Ts, seeds, extra, eq_tau=12, prod_tau=40, max_eq=200000, max_ev=600000,
            msd_mult=60, n_el=128, dump_seed=None, eq_check=True):
        for T in Ts:
            for s in seeds:
                dump = (dump_seed is not None and s == dump_seed)
                jobs.append({
                    "series": series, "L": L, "T": T, "seed": s, "extra": extra,
                    "eq_tau": eq_tau, "prod_tau": prod_tau, "max_eq": max_eq, "max_ev": max_ev,
                    "msd_mult": msd_mult, "n_el": n_el, "dump": dump, "eq_check": eq_check,
                })

    if batch in ("1", "all"):
        # Series 1: Baseline scalar uniform (Ozawa-Biroli PRL 2023)
        add("S1_unif_esh", 64, [0.10, 0.06, 0.04, 0.025, 0.018], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby", "--disorder", "uniform", "--p1", "1.0"],
            dump_seed=1, eq_tau=8, prod_tau=25, max_eq=100000, max_ev=320000, n_el=64)
        add("S1_unif_mf", 64, [0.10, 0.06, 0.04, 0.025], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "mf_shuffled", "--disorder", "uniform", "--p1", "1.0"],
            eq_tau=8, prod_tau=22, max_eq=60000, max_ev=180000, n_el=64)
        add("S1_unif_none", 64, [0.10, 0.06, 0.04, 0.025], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "none", "--disorder", "uniform", "--p1", "1.0"],
            eq_tau=8, prod_tau=22, max_eq=80000, max_ev=240000, n_el=64)

        # Series 2: Pure-Eshelby exponential/Weibull(k=1) yield threshold (p1=0.5, z0=1.0, E(x<=0)=0)
        add("S2_wsig05_z1_esh", 64, [0.20, 0.12, 0.08, 0.05, 0.032, 0.022], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby",
             "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "1.0"],
            dump_seed=1, eq_tau=8, prod_tau=25, max_eq=100000, max_ev=380000, msd_mult=40, n_el=64)
        add("S2_wsig05_z1_mf", 64, [0.20, 0.12, 0.08, 0.05, 0.032], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "mf_shuffled",
             "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "1.0"],
            eq_tau=8, prod_tau=22, max_eq=60000, max_ev=180000, n_el=64)

        # Series 3: Scale-matched pure-Eshelby Weibull(k=1) (p1=0.5, z0=0.5, exact z0/p1=1)
        add("S3_wsig05_z05_esh", 64, [0.30, 0.20, 0.14, 0.10], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby",
             "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "0.5"],
            dump_seed=1, eq_tau=6, prod_tau=20, max_eq=110000, max_ev=420000, msd_mult=35, n_el=64)
        add("S3_wsig05_z05_mf", 64, [0.30, 0.20, 0.14], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "mf_shuffled",
             "--disorder", "weibull_sigmay", "--p1", "0.5", "--p2", "1.0", "--p3", "0.05", "--z0", "0.5"],
            eq_tau=6, prod_tau=20, max_eq=70000, max_ev=220000, n_el=64)

    if batch in ("2", "all"):
        # Series 4: Hybrid exponential core barrier + finite mechanical ceiling (sig_mec=2.0)
        add("S4_expE0c_esh", 64, [0.25, 0.15, 0.09, 0.055], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby",
             "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0"],
            dump_seed=1, eq_tau=8, prod_tau=22, max_eq=90000, max_ev=280000, msd_mult=40, n_el=64)
        add("S4_expE0c_mf", 64, [0.25, 0.15, 0.09, 0.055], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "mf_shuffled",
             "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0"],
            eq_tau=6, prod_tau=20, max_eq=60000, max_ev=180000, n_el=64)
        add("S4_expE0c_none", 64, [0.60, 0.45, 0.36], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "none",
             "--disorder", "exp_E0_cap", "--p1", "0.3", "--p3", "2.0"],
            eq_tau=8, prod_tau=20, max_eq=70000, max_ev=220000, n_el=64)

        # Series 5: Hybrid Gaussian core barrier + finite mechanical ceiling (sig_mec=2.5)
        add("S5_gE0c_esh", 64, [0.25, 0.16, 0.09, 0.055, 0.035], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby",
             "--disorder", "gauss_E0_cap", "--p1", "0.0", "--p2", "0.4", "--p3", "2.5"],
            dump_seed=1, eq_tau=8, prod_tau=22, max_eq=90000, max_ev=280000, msd_mult=40, n_el=64)
        add("S5_gE0c_mf", 64, [0.25, 0.16, 0.09, 0.055], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "mf_shuffled",
             "--disorder", "gauss_E0_cap", "--p1", "0.0", "--p2", "0.4", "--p3", "2.5"],
            eq_tau=6, prod_tau=20, max_eq=60000, max_ev=180000, n_el=64)
        add("S5_gE0c_none", 64, [0.25, 0.16], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "none",
             "--disorder", "gauss_E0_cap", "--p1", "0.0", "--p2", "0.4", "--p3", "2.5"],
            eq_tau=8, prod_tau=20, max_eq=70000, max_ev=220000, n_el=64)

        # Series 6: Negative controls at L=64 (Gaussian threshold & lognormal stiffness)
        add("S6_gsig07_esh", 64, [0.20, 0.12, 0.07, 0.04], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby",
             "--disorder", "gauss_sigmay", "--p1", "1.0", "--p2", "0.7", "--p3", "0.05"],
            eq_tau=6, prod_tau=18, max_eq=70000, max_ev=220000, n_el=64)
        add("S6_lnK10_esh", 64, [0.25, 0.12, 0.07, 0.04], [1, 2],
            ["--model", "scalar", "--kmode", "ob_sample", "--coupling", "eshelby",
             "--disorder", "lognorm_K", "--p1", "1.0", "--p2", "1.0"],
            eq_tau=6, prod_tau=18, max_eq=70000, max_ev=220000, n_el=64)

        # Series 7: Full 2D tensorial verification (Tahaei et al. PRX 2023)
        add("S7_tens_unif", 64, [0.05, 0.03, 0.02, 0.015], [1, 2],
            ["--model", "tensor", "--unnorm_tensor", "--coupling", "eshelby",
             "--disorder", "uniform", "--p1", "1.0"],
            dump_seed=1, eq_tau=6, prod_tau=18, max_eq=60000, max_ev=180000, n_el=64)
        add("S7_tens_gE0c", 64, [0.25, 0.15, 0.10, 0.07, 0.05], [1, 2],
            ["--model", "tensor", "--unnorm_tensor", "--coupling", "eshelby",
             "--disorder", "gauss_E0_cap", "--p1", "0.0", "--p2", "0.4", "--p3", "2.0"],
            dump_seed=1, eq_tau=6, prod_tau=18, max_eq=60000, max_ev=180000, n_el=64)

    if batch in ("3", "all"):
        # Series 8: Finite-size scaling (L = 16, 32, 64, 128 — L=128 is 2x linear / 4x area beyond relied-on L=64)
        fss_specs = [
            ("FSS_unif_T004",    0.04, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","uniform","--p1","1.0"], 120000, 420000),
            ("FSS_wsig05_T008",  0.08, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","weibull_sigmay","--p1","0.5","--p2","1.0","--p3","0.05","--z0","1.0"], 180000, 600000),
            ("FSS_expE0c_T015",  0.15, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","exp_E0_cap","--p1","0.3","--p3","2.0"], 150000, 500000),
            ("FSS_gE0c_T009",    0.09, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","gauss_E0_cap","--p1","0.0","--p2","0.4","--p3","2.5"], 150000, 500000),
        ]
        for lab, T, extra, eq128, pr128 in fss_specs:
            add(lab, 16, [T], [1, 2, 3], extra, eq_tau=15, prod_tau=50, max_eq=60000, max_ev=180000, n_el=32)
            add(lab, 32, [T], [1, 2, 3], extra, eq_tau=12, prod_tau=45, max_eq=120000, max_ev=360000, n_el=64)
            add(lab, 64, [T], [1, 2, 3], extra, eq_tau=8, prod_tau=25, max_eq=100000, max_ev=300000, n_el=64)
            for s in [1, 2]:
                jobs.append({
                    "series": lab, "L": 128, "T": T, "seed": s, "extra": extra,
                    "eq_events": eq128, "prod_events": pr128,
                    "msd_mult": 40, "n_el": 64, "dump": False, "eq_check": True,
                })
        # Check S2_wsig05_z1_esh at T=0.032, L=128 (testing whether beta~0.94 at L=64 is finite-size burst!)
        jobs.append({
            "series": "FSS_wsig05_T0032_check", "L": 128, "T": 0.032, "seed": 1,
            "extra": ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","weibull_sigmay","--p1","0.5","--p2","1.0","--p3","0.05","--z0","1.0"],
            "eq_events": 180000, "prod_events": 650000,
            "msd_mult": 30, "n_el": 32, "dump": False, "eq_check": True,
        })
        # Series 9: Long-window stationarity (tau_h1 vs tau_h2, max_dP_halves) & diffusive-slope audit at L=32
        long_specs = [
            ("LONG_S1_unif",     0.04, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","uniform","--p1","1.0"]),
            ("LONG_S2_wsig05",   0.08, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","weibull_sigmay","--p1","0.5","--p2","1.0","--p3","0.05","--z0","1.0"]),
            ("LONG_S2_wsig05",   0.05, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","weibull_sigmay","--p1","0.5","--p2","1.0","--p3","0.05","--z0","1.0"]),
            ("LONG_S4_expE0c",   0.15, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","exp_E0_cap","--p1","0.3","--p3","2.0"]),
            ("LONG_S4_expE0c",   0.09, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","exp_E0_cap","--p1","0.3","--p3","2.0"]),
            ("LONG_S4_expE0c",   0.055,["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","exp_E0_cap","--p1","0.3","--p3","2.0"]),
            ("LONG_S5_gE0c",     0.16, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","gauss_E0_cap","--p1","0.0","--p2","0.4","--p3","2.5"]),
            ("LONG_S5_gE0c",     0.09, ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","gauss_E0_cap","--p1","0.0","--p2","0.4","--p3","2.5"]),
            ("LONG_S5_gE0c",     0.055,["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","gauss_E0_cap","--p1","0.0","--p2","0.4","--p3","2.5"]),
            ("LONG_S7_tens_gE0c",0.15, ["--model","tensor","--unnorm_tensor","--coupling","eshelby","--disorder","gauss_E0_cap","--p1","0.0","--p2","0.4","--p3","2.0"]),
            ("LONG_S7_tens_gE0c",0.10, ["--model","tensor","--unnorm_tensor","--coupling","eshelby","--disorder","gauss_E0_cap","--p1","0.0","--p2","0.4","--p3","2.0"]),
            ("LONG_S7_tens_gE0c",0.07, ["--model","tensor","--unnorm_tensor","--coupling","eshelby","--disorder","gauss_E0_cap","--p1","0.0","--p2","0.4","--p3","2.0"]),
        ]
        for lab, T, extra in long_specs:
            jobs.append({
                "series": lab, "L": 32, "T": T, "seed": 1, "extra": extra + ["--t_max_mult", "5"],
                "eq_tau": 15, "prod_tau": 60, "max_eq": 250000, "max_ev": 900000,
                "msd_mult": 100, "n_el": 64, "dump": False, "eq_check": True,
            })
        # Series 10: Uncapped hard_E0 aging / unbounded stress-diffusion audit (eq_events = 20k, 200k, 1.2M at L=32, T=0.08)
        for eq_ev in [20000, 200000, 1200000]:
            jobs.append({
                "series": f"AGING_gE0h_eq{eq_ev//1000}k", "L": 32, "T": 0.08, "seed": 1,
                "extra": ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","gauss_E0_hard","--p1","0.0","--p2","0.4"],
                "eq_events": eq_ev, "prod_events": 200000,
                "msd_mult": 50, "n_el": 32, "dump": False, "eq_check": True,
            })
        # Compare capped gauss_E0_cap(sig_mec=2.5) at the exact same eq_events = 20k, 200k, 1.2M (proves stationarity!)
        for eq_ev in [20000, 200000, 1200000]:
            jobs.append({
                "series": f"CAP_gE0c_eq{eq_ev//1000}k", "L": 32, "T": 0.08, "seed": 1,
                "extra": ["--model","scalar","--kmode","ob_sample","--coupling","eshelby","--disorder","gauss_E0_cap","--p1","0.0","--p2","0.4","--p3","2.5"],
                "eq_events": eq_ev, "prod_events": 200000,
                "msd_mult": 50, "n_el": 32, "dump": False, "eq_check": True,
            })

    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--batch", default="all", choices=["1", "2", "3", "all"])
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(os.path.join(args.outdir, "curves"), exist_ok=True)
    out_jsonl = os.path.join(args.outdir, f"prod_batch{args.batch}.jsonl")

    done = set()
    if os.path.exists(out_jsonl):
        with open(out_jsonl) as f:
            for ln in f:
                try:
                    d = json.loads(ln)
                    done.add((d["series"], d["L"], round(d["T"], 6), d["seed"]))
                except Exception:
                    pass
    jobs = get_jobs(args.batch)
    print(f"Batch {args.batch}: {len(jobs)} jobs ({len(done)} done).", flush=True)

    t0 = time.time()
    with open(out_jsonl, "a") as f:
        for i, j in enumerate(jobs):
            key = (j["series"], j["L"], round(j["T"], 6), j["seed"])
            if key in done:
                continue
            cmd = [args.bin, "--L", str(j["L"]), "--T", str(j["T"]), "--seed", str(j["seed"]),
                   "--n_el_tracers", str(j["n_el"]), "--msd_mult", str(j["msd_mult"])]
            if j.get("eq_check", True):
                cmd.append("--eq_check")
            if "eq_events" in j:
                cmd += ["--eq_events", str(j["eq_events"]), "--prod_events", str(j["prod_events"])]
            else:
                cmd += ["--eq_tau", str(j["eq_tau"]), "--prod_tau", str(j["prod_tau"]),
                        "--max_eq_events", str(j["max_eq"]), "--max_events", str(j["max_ev"])]
            if j.get("dump"):
                pref = os.path.join(args.outdir, "curves", f"{j['series']}_L{j['L']}_T{j['T']}")
                cmd += ["--dump_curves", "--out", pref]
            cmd += j["extra"]

            tj = time.time()
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
            dt = time.time() - tj
            if p.returncode != 0:
                print(f"FAIL [{i+1}/{len(jobs)}] {key}: {p.stderr}", file=sys.stderr, flush=True)
                continue
            d = json.loads(p.stdout.strip().splitlines()[-1])
            d["series"] = j["series"]
            d["wall_s"] = round(dt, 2)
            f.write(json.dumps(d) + "\n")
            f.flush()
            print(f"[{i+1:2d}/{len(jobs)}] {j['series']:18s} L={j['L']:3d} T={j['T']:5.3f} s={j['seed']} "
                  f"({dt:5.1f}s) tau={d['tau_alpha']:9.2e} b={d['beta_10_90']:.3f} rm={d['rmse_10_90']:.4f} "
                  f"chi4={d['chi4_peak']:5.1f} Dh*t={d['D_hop_tau']:5.3f} Do*t={d['D_onsite_tau']:6.3f} "
                  f"Dt*t={d['D_tot_tau']:6.3f} stdS={d['std_sig']:.2f} sl={d['slope_hop']:.2f} dP={d['max_dP_halves']:.3f}",
                  flush=True)
    print(f"Batch {args.batch} DONE in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

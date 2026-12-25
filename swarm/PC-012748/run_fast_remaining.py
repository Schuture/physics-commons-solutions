#!/usr/bin/env python3
"""Hard-timeout parallel runner for remaining PC-012748 experiments (exp1, exp3, exp2, exp6).
Strict 2-CPU-core cap; per-job timeout prevents any single stiff case from blocking the batch.
"""
import concurrent.futures
import os
import subprocess
import time
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(BASE_DIR, "cd_sim")
DATA = os.path.join(BASE_DIR, "data")
os.makedirs(DATA, exist_ok=True)

NET_BASE = "N_I=24 N_V=24 N_He=8 N_VH=12 rtol=1e-4 atol=1e6 max_exact_pulses=10 macro_rel_tol=0.04"
HEADER = (
    "tag,T0,pulsed,tau_p,t_off,K_avg,K_inst,t_end,dpa,"
    "C_I1,C_V1,C_He1,N_Icl,mean_Icl,N_Vcl,mean_Vcl,N_HV,mean_V_HV,mean_He_HV,swelling,"
    "f_tail_I,f_tail_V,f_tail_HV,cons_I,cons_V,cons_He,R_IV,S_I,S_V,S_He,"
    "n_steps,n_exact,n_macro,wall_s"
)


def run_jobs_with_timeout(jobs, out_csv, n_workers=2, per_job_timeout=35):
    t0 = time.time()
    rows = []
    timeouts = []

    def run_one(args):
        tag = args.split()[0]
        try:
            p = subprocess.run(
                [BIN, "--no-header"] + args.split(),
                text=True, capture_output=True, timeout=per_job_timeout, check=True,
            )
            return p.stdout.strip(), None
        except Exception as e:
            return None, f"{tag}: {type(e).__name__}"

    with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as ex:
        for res, err in ex.map(run_one, jobs):
            if res:
                rows.append(res)
            if err:
                timeouts.append(err)

    with open(out_csv, "w") as f:
        f.write(HEADER + "\n")
        for r in rows:
            f.write(r + "\n")
    dt = time.time() - t0
    print(f"[DONE] {os.path.basename(out_csv)}: {len(rows)}/{len(jobs)} ok, {len(timeouts)} skipped in {dt:.1f}s", flush=True)
    if timeouts:
        print("  skipped:", ", ".join(timeouts[:10]), flush=True)


def build_exp1():
    """He et al. (2024) Scenario 1 & 2 at 373, 573, 773 K, t=200 s (and 1000 s for 1 Hz),
    comparing DFT Eb(He1V1)=2.30 eV vs Xolotl 0.873 eV."""
    jobs = []
    for eb_label, eb_val in [("dft", 2.30), ("xol", -1.0)]:
        for T in [373, 573, 773]:
            for f in [1, 2, 5, 10]:
                K_avg = 4.2e-8 * f
                tp = 1e-6; toff = 1.0 / f - tp
                jobs.append(f"tag=s1_{eb_label}_T{T}_f{f}_cont T0={T} pulsed=0 K_avg={K_avg:.6e} total_time=200 Eb_He1V1={eb_val} {NET_BASE}")
                jobs.append(f"tag=s1_{eb_label}_T{T}_f{f}_puls T0={T} pulsed=1 K_avg={K_avg:.6e} tau_p={tp} t_off={toff:.8f} total_time=200 Eb_He1V1={eb_val} {NET_BASE}")
            for f in [0.1, 0.5, 2, 5, 10]:
                K_avg = 4.2e-8
                tp = 1e-6; toff = 1.0 / f - tp
                jobs.append(f"tag=s2_{eb_label}_T{T}_f{f}_puls T0={T} pulsed=1 K_avg={K_avg:.6e} tau_p={tp} t_off={toff:.8f} total_time=200 Eb_He1V1={eb_val} {NET_BASE}")
            # Also 1000 s at 1 Hz (Scenario 1/2 baseline)
            jobs.append(f"tag=s1_{eb_label}_T{T}_f1_1000_cont T0={T} pulsed=0 K_avg=4.2e-8 total_time=1000 Eb_He1V1={eb_val} {NET_BASE}")
            jobs.append(f"tag=s1_{eb_label}_T{T}_f1_1000_puls T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=1000 Eb_He1V1={eb_val} {NET_BASE}")
    return jobs


def build_exp3():
    """Dense (T, f) map at fixed K_avg=4.2e-8, t=100 s, tau_p=1 us, DFT vs Xolotl."""
    jobs = []
    Ts = [300, 373, 450, 500, 573, 650, 725, 773, 850]
    fs = [0.1, 0.5, 1.0, 5.0, 20.0]
    for T in Ts:
        jobs.append(f"tag=tf_dft_T{T}_cont T0={T} pulsed=0 K_avg=4.2e-8 total_time=100 Eb_He1V1=2.30 {NET_BASE}")
        jobs.append(f"tag=tf_xol_T{T}_cont T0={T} pulsed=0 K_avg=4.2e-8 total_time=100 Eb_He1V1=-1 {NET_BASE}")
        for f in fs:
            tp = 1e-6; toff = 1.0 / f - tp
            jobs.append(f"tag=tf_dft_T{T}_f{f} T0={T} pulsed=1 K_avg=4.2e-8 tau_p={tp} t_off={toff:.8f} total_time=100 Eb_He1V1=2.30 {NET_BASE}")
            jobs.append(f"tag=tf_xol_T{T}_f{f} T0={T} pulsed=1 K_avg=4.2e-8 tau_p={tp} t_off={toff:.8f} total_time=100 Eb_He1V1=-1 {NET_BASE}")
    return jobs


def build_exp2():
    """2D (tau_p, t_off) map at fixed K_avg=1e-6 dpa/s (DEMO-like) at dpa=1e-4 (100 s),
    plus substantial fluence trajectories: 0.01, 0.1, and 1.0 dpa (pulsed vs steady)."""
    jobs = []
    tau_ps = [1e-8, 1e-6, 1e-4, 1e-2]
    t_offs = [1e-6, 1e-4, 1e-2, 1.0]
    for T in [373, 573, 773]:
        for dpa in [1e-4, 1e-3, 1e-2, 0.1, 1.0]:
            jobs.append(f"tag=demo_cont_T{T}_d{dpa} T0={T} pulsed=0 K_avg=1e-6 total_dpa={dpa} {NET_BASE}")
        for tp in tau_ps:
            for toff in t_offs:
                if tp / (tp + toff) > 0.999:
                    continue
                jobs.append(f"tag=demo_T{T}_tp{tp:.0e}_to{toff:.0e} T0={T} pulsed=1 K_avg=1e-6 tau_p={tp} t_off={toff} total_dpa=1e-4 {NET_BASE}")
        # Substantial fluence at K_avg=1e-6 dpa/s (longer pulse/spacing so exact/macro runs fast in <35s)
        for tp, toff in [(1e-3, 1.0), (1e-2, 1.0), (1e-1, 0.9)]:
            jobs.append(f"tag=hi_T{T}_tp{tp:.0e}_to{toff:.0e}_d0.01 T0={T} pulsed=1 K_avg=1e-6 tau_p={tp} t_off={toff} total_dpa=0.01 {NET_BASE}")
            jobs.append(f"tag=hi_T{T}_tp{tp:.0e}_to{toff:.0e}_d0.1 T0={T} pulsed=1 K_avg=1e-6 tau_p={tp} t_off={toff} total_dpa=0.1 {NET_BASE}")
        jobs.append(f"tag=hi_T{T}_tp1e-1_to9e-1_d1.0 T0={T} pulsed=1 K_avg=1e-6 tau_p=1e-1 t_off=0.9 total_dpa=1.0 {NET_BASE}")
        jobs.append(f"tag=hi_T{T}_tp1e-2_to99e-2_d1.0 T0={T} pulsed=1 K_avg=1e-6 tau_p=1e-2 t_off=0.99 total_dpa=1.0 {NET_BASE}")
        # Also life steady vs pulsed at 1e-4 dpa (2380 s)
        jobs.append(f"tag=life_cont_T{T}_d1e-4 T0={T} pulsed=0 K_avg=4.2e-8 total_dpa=1e-4 {NET_BASE}")
        jobs.append(f"tag=life_T{T}_tp1e-6_to1_d1e-4 T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_dpa=1e-4 {NET_BASE}")
    return jobs


def build_exp6():
    """Latin Hypercube Sampling (N=36) over 10 Fe-9Cr physical parameters at 373, 573, 773 K (1 Hz, t=50 s)."""
    rng = np.random.default_rng(20261225)
    N = 36
    specs = [
        ("Em_V1", 0.53, 0.67),
        ("Em_I1", 0.22, 0.34),
        ("Em_He1", 0.05, 0.11),
        ("Eb_He1V1", 0.87, 2.50),
        ("Eb_I2", 0.68, 0.98),
        ("Eb_V_surf", 2.34, 2.84),
        ("bias_I", 1.05, 1.25),
        ("xi_surv", 0.15, 0.50),
        ("f_I_cl", 0.00, 0.50),
        ("f_V_cl", 0.00, 0.40),
    ]
    samples = {}
    for name, lo, hi in specs:
        perm = rng.permutation(N)
        u = (perm + rng.random(N)) / N
        samples[name] = lo + (hi - lo) * u
    with open(os.path.join(DATA, "lhs_params.csv"), "w") as f:
        f.write("sample," + ",".join(s[0] for s in specs) + "\n")
        for i in range(N):
            f.write(f"{i}," + ",".join(f"{samples[s[0]][i]:.6f}" for s in specs) + "\n")
    jobs = []
    for i in range(N):
        pstr = " ".join(f"{s[0]}={samples[s[0]][i]:.6f}" for s in specs)
        for T in [373, 573, 773]:
            jobs.append(f"tag=uq_{i}_T{T}_cont T0={T} pulsed=0 K_avg=4.2e-8 total_time=50 {pstr} {NET_BASE}")
            jobs.append(f"tag=uq_{i}_T{T}_f1.0 T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=50 {pstr} {NET_BASE}")
    return jobs


if __name__ == "__main__":
    run_jobs_with_timeout(build_exp1(), os.path.join(DATA, "exp1_benchmark.csv"), n_workers=2, per_job_timeout=45)
    run_jobs_with_timeout(build_exp3(), os.path.join(DATA, "exp3_T_freq.csv"), n_workers=2, per_job_timeout=30)
    run_jobs_with_timeout(build_exp2(), os.path.join(DATA, "exp2_duration_spacing.csv"), n_workers=2, per_job_timeout=40)
    run_jobs_with_timeout(build_exp6(), os.path.join(DATA, "exp6_lhs_uq.csv"), n_workers=2, per_job_timeout=25)
    print("ALL FAST REMAINING EXPERIMENTS COMPLETE!", flush=True)

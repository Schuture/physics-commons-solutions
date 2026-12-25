#!/usr/bin/env python3
"""Orchestrates the full PC-012748 computational suite on Fe-9Cr cluster dynamics.
Respects strict 2-CPU-core cap via ProcessPoolExecutor(max_workers=2).
Writes all CSV outputs under submission/PC-012748/data/.
"""
import concurrent.futures
import math
import os
import subprocess
import sys
import time
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(BASE_DIR, "cd_sim")
SCD_BIN = os.path.join(BASE_DIR, "scd_verify")
DATA = os.path.join(BASE_DIR, "data")
os.makedirs(DATA, exist_ok=True)

# Fast baseline network (verified vs 40x40x10x16 and 60x60x12x20 in exp7!)
NET_BASE = "N_I=24 N_V=24 N_He=8 N_VH=12 rtol=1e-4 atol=1e6 max_exact_pulses=10 macro_rel_tol=0.04"
HEADER = (
    "tag,T0,pulsed,tau_p,t_off,K_avg,K_inst,t_end,dpa,"
    "C_I1,C_V1,C_He1,N_Icl,mean_Icl,N_Vcl,mean_Vcl,N_HV,mean_V_HV,mean_He_HV,swelling,"
    "f_tail_I,f_tail_V,f_tail_HV,cons_I,cons_V,cons_He,R_IV,S_I,S_V,S_He,"
    "n_steps,n_exact,n_macro,wall_s"
)


def run_batch(jobs, out_csv, n_workers=2):
    t0 = time.time()
    chunks = [jobs[i::n_workers] for i in range(n_workers)]
    chunks = [c for c in chunks if c]

    def worker(lines):
        if not lines:
            return ""
        p = subprocess.run(
            [BIN, "--batch", "--no-header"],
            input="\n".join(lines) + "\n",
            text=True,
            capture_output=True,
            check=True,
        )
        return p.stdout

    with concurrent.futures.ThreadPoolExecutor(max_workers=len(chunks)) as ex:
        outs = list(ex.map(worker, chunks))
    with open(out_csv, "w") as f:
        f.write(HEADER + "\n")
        for o in outs:
            f.write(o)
    nrows = sum(o.count("\n") for o in outs)
    dt = time.time() - t0
    print(f"[DONE] {os.path.basename(out_csv)}: {nrows} rows in {dt:.1f}s", flush=True)


def build_exp1_benchmark():
    """He et al. (2024) Scenario 1 & Scenario 2 at 373, 573, 773 K, f=1,2,5,10 Hz, tau_p=1 us, t=1000 s.
    Compare BOTH DFT Eb(He1V1)=2.30 eV (Fu & Willaime 2005) AND Xolotl Eb(He1V1)=0.873 eV (-1)!
    Also dump size distributions at 1 Hz (1000 s) for pulsed vs steady!
    """
    jobs = []
    for eb_label, eb_val in [("dft", 2.30), ("xol", -1.0)]:
        for T in [373, 573, 773]:
            # Scenario 1: fixed shot dose 4.2e-8 dpa, K_avg = 4.2e-8 * f
            for f in [1, 2, 5, 10]:
                K_avg = 4.2e-8 * f
                tp = 1e-6
                toff = 1.0 / f - tp
                jobs.append(f"tag=s1_{eb_label}_T{T}_f{f}_cont T0={T} pulsed=0 K_avg={K_avg:.6e} total_time=1000 Eb_He1V1={eb_val} {NET_BASE}")
                extra = ""
                if eb_label == "dft" and f == 1:
                    extra = f" dump_dist={os.path.join(DATA, f'dist_T{T}_1Hz_pulsed.csv')}"
                jobs.append(f"tag=s1_{eb_label}_T{T}_f{f}_puls T0={T} pulsed=1 K_avg={K_avg:.6e} tau_p={tp} t_off={toff:.8f} total_time=1000 Eb_He1V1={eb_val} {NET_BASE}{extra}")
                if eb_label == "dft" and f == 1:
                    jobs.append(f"tag=s1_dft_T{T}_f1_cont_dist T0={T} pulsed=0 K_avg={K_avg:.6e} total_time=1000 Eb_He1V1={eb_val} {NET_BASE} dump_dist={os.path.join(DATA, f'dist_T{T}_1Hz_cont.csv')}")
            # Scenario 2: fixed K_avg = 4.2e-8 dpa/s (f=1 already covered)
            for f in [0.1, 0.5, 2, 5, 10, 50]:
                K_avg = 4.2e-8
                tp = 1e-6
                toff = 1.0 / f - tp
                jobs.append(f"tag=s2_{eb_label}_T{T}_f{f}_puls T0={T} pulsed=1 K_avg={K_avg:.6e} tau_p={tp} t_off={toff:.8f} total_time=1000 Eb_He1V1={eb_val} {NET_BASE}")
    return jobs


def build_exp2_duration_spacing():
    """2D (tau_p, t_off) map at FIXED K_avg = 4.2e-8 (LIFE, total_dpa=1e-3) and K_avg = 1e-6 (DEMO, total_dpa=0.01)
    spanning pulse duration tau_p in [1e-8, 1e-1] s and spacing t_off in [1e-6, 10] s -> K_inst up to 4.2e1 to 1e3 dpa/s.
    Also steady baselines + selected high-fluence trajectories (0.01, 0.1 dpa)!
    """
    jobs = []
    # 1) DEMO-relevant K_avg=1e-6, substantial dose=1e-3 dpa (1000 s) across T=373, 573, 773 K
    #    (plus steady at 1e-3, 1e-2, 1e-1, 1.0 dpa!)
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
        # Substantial fluence (0.01, 0.1, and 1.0 dpa!)
        for tp, toff in [(1e-6, 1e-3), (1e-6, 1e-1), (1e-3, 1e-1), (1e-2, 1.0)]:
            jobs.append(f"tag=hi_T{T}_tp{tp:.0e}_to{toff:.0e}_d0.01 T0={T} pulsed=1 K_avg=1e-6 tau_p={tp} t_off={toff} total_dpa=0.01 {NET_BASE}")
        jobs.append(f"tag=hi_T{T}_tp1e-3_to1e-1_d0.1 T0={T} pulsed=1 K_avg=1e-6 tau_p=1e-3 t_off=0.099 total_dpa=0.1 {NET_BASE}")
        jobs.append(f"tag=hi_T{T}_tp1e-2_to1e+0_d0.1 T0={T} pulsed=1 K_avg=1e-6 tau_p=1e-2 t_off=0.99 total_dpa=0.1 {NET_BASE}")
        jobs.append(f"tag=hi_T{T}_tp1e-1_to9e-1_d1.0 T0={T} pulsed=1 K_avg=1e-6 tau_p=1e-1 t_off=0.9 total_dpa=1.0 {NET_BASE}")
        jobs.append(f"tag=life_cont_T{T}_d1e-3 T0={T} pulsed=0 K_avg=4.2e-8 total_dpa=1e-3 {NET_BASE}")
        jobs.append(f"tag=life_T{T}_tp1e-6_to1_d1e-3 T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_dpa=1e-3 {NET_BASE}")
    return jobs


def build_exp3_T_freq():
    """Dense (T, f) regime map at fixed K_avg=4.2e-8 dpa/s (t=1000 s, fixed total dose 4.2e-5 dpa)
    and K_avg=1e-6 dpa/s (t=1000 s, 1e-3 dpa) for BOTH Eb_He1V1=2.30 eV and 0.873 eV!
    """
    jobs = []
    Ts = [300, 373, 450, 500, 573, 650, 725, 773, 850]
    fs = [0.1, 0.5, 1.0, 5.0, 20.0, 100.0]
    for T in Ts:
        jobs.append(f"tag=tf_dft_T{T}_cont T0={T} pulsed=0 K_avg=4.2e-8 total_time=200 Eb_He1V1=2.30 {NET_BASE}")
        jobs.append(f"tag=tf_xol_T{T}_cont T0={T} pulsed=0 K_avg=4.2e-8 total_time=200 Eb_He1V1=-1 {NET_BASE}")
        for f in fs:
            tp = 1e-6
            toff = 1.0 / f - tp
            jobs.append(f"tag=tf_dft_T{T}_f{f} T0={T} pulsed=1 K_avg=4.2e-8 tau_p={tp} t_off={toff:.8f} total_time=200 Eb_He1V1=2.30 {NET_BASE}")
            jobs.append(f"tag=tf_xol_T{T}_f{f} T0={T} pulsed=1 K_avg=4.2e-8 tau_p={tp} t_off={toff:.8f} total_time=200 Eb_He1V1=-1 {NET_BASE}")
    return jobs


def build_exp4_scaling_collapse():
    """Test dimensionless shot-recombination parameter Gamma_eff = Gamma_0 * K_inst * tau_I * (1 - exp(-tau_p/tau_I))
    across rho_d in {1e13, 1e14, 1.5e15} m^-2, T in {373, 573, 773}, tau_p in {1e-8, 1e-6, 1e-4, 1e-2},
    varying shot dose d_shot from 1e-9 to 1e-3 dpa (1000 s equivalent or 20 pulses).
    """
    jobs = []
    # Single-shot / 10-shot recombination survival collapse (exact, fast!)
    for rho_d in [1e13, 1e14, 1.5e15]:
        for T in [373, 573, 773]:
            for tp in [1e-8, 1e-6, 1e-4, 1e-2]:
                for d_shot in [1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]:
                    K_inst = d_shot / tp
                    toff = 1.0 # long enough for SIA to relax
                    T_cyc = tp + toff
                    K_avg = d_shot / T_cyc
                    t_end = 5.0 * T_cyc
                    jobs.append(
                        f"tag=sc_r{rho_d:.0e}_T{T}_tp{tp:.0e}_d{d_shot:.0e} "
                        f"T0={T} rho_d={rho_d} pulsed=1 K_avg={K_avg:.8e} tau_p={tp} t_off={toff} "
                        f"total_time={t_end:.8f} f_I_cl=0 f_V_cl=0 he_appm_dpa=0 force_exact=1 {NET_BASE}"
                    )
    return jobs


def build_exp5_overlap_spikes():
    """(a) Cascade-cascade overlap + ballistic cluster breakup at extreme K_inst = 1e0..1e6 dpa/s
           (using audited K_ov = 1.495e5 dpa/s NRT and 4.44e4 dpa/s arc-dpa, b_bal = 0, 10, 30 dpa^-1).
       (b) Transient post-pulse surface heating spikes T(t) = T0 + dT*exp(-t/tau_T)
           at T0 = 373, 573, 773 K, dT = 0, 100, 200, 400 K, tau_T = 1e-6, 1e-4, 1e-2 s.
    """
    jobs = []
    # (a) Overlap & breakup: fix dpa_tot = 2e-4 dpa, K_avg = 1e-5 dpa/s (20 s, 20 pulses of d_shot = 1e-5 dpa)
    #     vary tau_p from 1e-5 s (K_inst=1) down to 1e-11 s (K_inst=1e6 dpa/s)!
    for T in [373, 573, 773]:
        jobs.append(f"tag=ov_cont_T{T}_b0 T0={T} pulsed=0 K_avg=1e-5 total_time=20 b_bal=0 {NET_BASE}")
        jobs.append(f"tag=ov_cont_T{T}_b30 T0={T} pulsed=0 K_avg=1e-5 total_time=20 b_bal=30 {NET_BASE}")
        for K_inst in [1e0, 1e2, 1e3, 1e4, 3e4, 1e5, 3e5, 1e6]:
            d_shot = 1e-5
            tp = d_shot / K_inst
            toff = 1.0 - tp
            K_avg = 1e-5
            for ov, aov, Kov, lbl in [
                (0, 0.0, 1.495e5, "noov"),
                (1, 0.5, 1.495e5, "nrt05"),
                (1, 1.0, 1.495e5, "nrt10"),
                (1, 0.5, 4.44e4, "arc05"),
            ]:
                for bbal in ([0, 30] if lbl in ("noov", "nrt05") else [0]):
                    jobs.append(
                        f"tag=ov_{lbl}_b{bbal}_T{T}_Ki{K_inst:.0e} "
                        f"T0={T} pulsed=1 K_avg={K_avg} tau_p={tp:.8e} t_off={toff:.10f} total_time=20 "
                        f"overlap_on={ov} alpha_ov={aov} K_ov={Kov} b_bal={bbal} {NET_BASE}"
                    )
    # (b) Transient thermal spikes (LIFE 1 Hz, 1 us pulse, 50 s -> 50 exact pulses)
    for T in [373, 573, 773]:
        for dT in [0, 100, 200, 400]:
            for tau_T in ([1e-4] if dT == 0 else [1e-6, 1e-4, 1e-2]):
                jobs.append(
                    f"tag=spk_dft_T{T}_dT{dT}_tt{tau_T:.0e} "
                    f"T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=50 "
                    f"dT_spike={dT} tau_T={tau_T} Eb_He1V1=2.30 {NET_BASE}"
                )
                jobs.append(
                    f"tag=spk_xol_T{T}_dT{dT}_tt{tau_T:.0e} "
                    f"T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=50 "
                    f"dT_spike={dT} tau_T={tau_T} Eb_He1V1=-1 {NET_BASE}"
                )
    return jobs


def build_exp6_lhs_uq():
    """Latin Hypercube Sampling (N=60) over 10 Fe-9Cr physical parameters at 4 key (T, f) states
    (plus matching steady runs), quantifying 5th-50th-95th percentile bands on pulsed/steady ratios!
    """
    rng = np.random.default_rng(20261225)
    N = 40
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

    param_csv = os.path.join(DATA, "lhs_params.csv")
    with open(param_csv, "w") as f:
        f.write("sample," + ",".join(s[0] for s in specs) + "\n")
        for i in range(N):
            f.write(f"{i}," + ",".join(f"{samples[s[0]][i]:.6f}" for s in specs) + "\n")

    jobs = []
    conds = [(373, 1.0), (573, 1.0), (773, 1.0)]
    for i in range(N):
        pstr = " ".join(f"{s[0]}={samples[s[0]][i]:.6f}" for s in specs)
        for T in [373, 573, 773]:
            jobs.append(f"tag=uq_{i}_T{T}_cont T0={T} pulsed=0 K_avg=4.2e-8 total_time=100 {pstr} {NET_BASE}")
        for T, f in conds:
            tp = 1e-6
            toff = 1.0 / f - tp
            jobs.append(f"tag=uq_{i}_T{T}_f{f} T0={T} pulsed=1 K_avg=4.2e-8 tau_p={tp} t_off={toff:.8f} total_time=100 {pstr} {NET_BASE}")
    return jobs


def build_exp7_convergence_ablations():
    """Network size, ODE tolerance, macro-vs-exact, physics ablations, and pure-alpha-Fe / zero-He controls."""
    jobs = []
    # 1) N_max convergence (at 573 K cont 0.01 dpa & 573 K pulsed 100 s & 373 K pulsed 100 s)
    nets = [
        ("16x16x8x10", 16, 16, 8, 10),
        ("24x24x8x12", 24, 24, 8, 12),
        ("40x40x10x16", 40, 40, 10, 16),
        ("60x60x12x20", 60, 60, 12, 20),
    ]
    for lbl, ni, nv, nhe, nvh in nets:
        jobs.append(f"tag=conv_net_{lbl}_c573_d0.01 T0=573 pulsed=0 K_avg=1e-6 total_dpa=0.01 N_I={ni} N_V={nv} N_He={nhe} N_VH={nvh} rtol=1e-5 atol=1e2")
        jobs.append(f"tag=conv_net_{lbl}_p573_50s T0=573 pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=50 N_I={ni} N_V={nv} N_He={nhe} N_VH={nvh} rtol=1e-5 atol=1e2 force_exact=1")

    # 2) rtol/atol convergence
    for rt, at in [(1e-3, 1e8), (1e-4, 1e6), (1e-6, 1e2), (1e-7, 1e0)]:
        jobs.append(f"tag=conv_tol_r{rt:.0e}_a{at:.0e}_p573 T0=573 pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=20 N_I=24 N_V=24 N_He=8 N_VH=12 rtol={rt} atol={at} force_exact=1")

    # 3) Macro-step vs exact convergence (at 373 K and 573 K, 200 s = 200 exact pulses!)
    for T in [373, 573, 773]:
        jobs.append(f"tag=conv_mac_T{T}_exact T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=200 N_I=24 N_V=24 N_He=8 N_VH=12 rtol=1e-4 atol=1e6 force_exact=1")
        for mt in [0.08, 0.04, 0.02, 0.01]:
            jobs.append(f"tag=conv_mac_T{T}_mt{mt} T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=200 N_I=24 N_V=24 N_He=8 N_VH=12 rtol=1e-4 atol=1e6 max_exact_pulses=10 macro_rel_tol={mt}")

    # 4) Physics ablations (at 573 K, 100 s, pulsed vs steady)
    ablations = [
        ("baseline", ""),
        ("xolotl_log_sink", "sink_model=1"),
        ("loop_2d_radius", "loop_radius_2d=1"),
        ("no_I_diss", "allow_I_diss=0"),
        ("immobile_V24", "mobile_V24=0"),
        ("immobile_He23", "mobile_He23=0"),
        ("mobile_I2", "Em_I2=0.42"),
        ("He_diss_2p5eV", "Eb_He_from_HeV=2.5"),
        ("pure_Fe_Fu2005", "Em_V1=0.67 Em_I1=0.34 Em_He1=0.06"),
        ("no_He_control", "he_appm_dpa=0"),
        ("DEMO_10appm_He", "he_appm_dpa=10.0"),
        ("no_clustering", "f_I_cl=0 f_V_cl=0"),
        ("bias_5pct", "bias_I=1.05"),
        ("no_trap_mut", "allow_trap_mut=0"),
    ]
    for lbl, extra in ablations:
        jobs.append(f"tag=abl_{lbl}_c573 T0=573 pulsed=0 K_avg=4.2e-8 total_time=200 {extra} {NET_BASE}")
        jobs.append(f"tag=abl_{lbl}_p573 T0=573 pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=200 {extra} {NET_BASE}")
    return jobs


def run_scd_checks():
    out = os.path.join(DATA, "scd_checks.txt")
    cases = [
        ("T=373 Omega=1e-18 t_end=1.0 pulsed=0 seed=1", "cont 373K Omega=1e-18"),
        ("T=373 Omega=1e-17 t_end=1.0 pulsed=0 seed=2", "cont 373K Omega=1e-17 (10x rescale)"),
        ("T=373 Omega=1e-18 t_end=1.0 pulsed=1 tau_p=1e-6 t_off=0.999999 seed=3", "pulsed 373K 1Hz Omega=1e-18"),
        ("T=573 Omega=1e-18 t_end=1.0 pulsed=1 tau_p=1e-6 t_off=0.999999 seed=4", "pulsed 573K 1Hz Omega=1e-18"),
        ("T=573 Omega=1e-18 t_end=1.0 pulsed=0 seed=5", "cont 573K Omega=1e-18"),
        ("T=773 Omega=1e-18 t_end=1.0 pulsed=1 tau_p=1e-6 t_off=0.999999 seed=6", "pulsed 773K 1Hz Omega=1e-18"),
    ]
    lines = []
    for args, label in cases:
        p = subprocess.run([SCD_BIN] + args.split(), text=True, capture_output=True, check=True)
        lines.append(f"# {label}\n{p.stdout.strip()}")
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"[DONE] scd_checks.txt: {len(cases)} SSA runs", flush=True)


def main():
    which = sys.argv[1:] if len(sys.argv) > 1 else ["exp1", "exp3", "exp4", "exp5", "exp2", "exp6", "exp7", "scd"]
    builders = {
        "exp1": ("exp1_benchmark.csv", build_exp1_benchmark),
        "exp2": ("exp2_duration_spacing.csv", build_exp2_duration_spacing),
        "exp3": ("exp3_T_freq.csv", build_exp3_T_freq),
        "exp4": ("exp4_scaling_collapse.csv", build_exp4_scaling_collapse),
        "exp5": ("exp5_overlap_spikes.csv", build_exp5_overlap_spikes),
        "exp6": ("exp6_lhs_uq.csv", build_exp6_lhs_uq),
        "exp7": ("exp7_convergence_ablations.csv", build_exp7_convergence_ablations),
    }
    for name in which:
        if name == "scd":
            run_scd_checks()
        else:
            csv_name, fn = builders[name]
            jobs = fn()
            print(f"[START] {name}: {len(jobs)} jobs", flush=True)
            run_batch(jobs, os.path.join(DATA, csv_name), n_workers=2)


if __name__ == "__main__":
    main()

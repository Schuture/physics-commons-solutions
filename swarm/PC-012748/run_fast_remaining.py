#!/usr/bin/env python3
"""Optional reproduction of the earlier exploratory data, separate from run_suite.

Re-run the saved tags only, with the historical numerical settings. Timing is
machine-dependent. These historical macro runs are unsuitable for trace ratios.
Use one process and write to a new directory, never over the corrected tables.
"""
import argparse
import csv
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parent
BIN = str(ROOT / "cd_sim")
SCD_BIN = str(ROOT / "scd_verify")
DATA = str(ROOT / "replayed_screening")
NET_BASE = ("N_I=24 N_V=24 N_He=8 N_VH=12 rtol=1e-4 atol=1e6 "
            "max_exact_pulses=10 macro_rel_tol=0.04")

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


def build_exp4_scaling_collapse():
    """Test dimensionless shot-recombination parameter Gamma_eff = Gamma_0 * K_inst * tau_I * (1 - exp(-tau_p/tau_I))
    across rho_d in {1e13, 1e14, 1.5e15} m^-2, T in {373, 573, 773}, tau_p in {1e-8, 1e-6, 1e-4, 1e-2},
    varying shot dose d_shot from 1e-8 to 1e-3 dpa (5 pulses).
    """
    jobs = []
    # Five cycles at each parameter point, with cycle extrapolation disabled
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
    # (b) Transient thermal spikes (1 Hz, 1 us pulse, 50 s)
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


def build_exp7_convergence_ablations():
    """Network size, ODE tolerance, macro-vs-exact, physics ablations, and pure-alpha-Fe / zero-He controls."""
    jobs = []
    # 1) N_max convergence (at 573 K cont 0.01 dpa & 573 K pulsed 50 s)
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

    # 3) Macro-step vs exact convergence (at 373, 573 and 773 K, 200 s)
    for T in [373, 573, 773]:
        jobs.append(f"tag=conv_mac_T{T}_exact T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=200 N_I=24 N_V=24 N_He=8 N_VH=12 rtol=1e-4 atol=1e6 force_exact=1")
        for mt in [0.08, 0.04, 0.02, 0.01]:
            jobs.append(f"tag=conv_mac_T{T}_mt{mt} T0={T} pulsed=1 K_avg=4.2e-8 tau_p=1e-6 t_off=0.999999 total_time=200 N_I=24 N_V=24 N_He=8 N_VH=12 rtol=1e-4 atol=1e6 max_exact_pulses=10 macro_rel_tol={mt}")

    # 4) Physics ablations (at 573 K, 200 s, pulsed vs steady)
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


ARCHIVE = {
    "exp1": ("screening/exp1_benchmark_other.csv", build_exp1),
    "exp3": ("exp3_T_freq.csv", build_exp3),
    "exp4": ("exp4_scaling_collapse.csv", build_exp4_scaling_collapse),
    "exp5": ("exp5_overlap_spikes.csv", build_exp5_overlap_spikes),
    "exp7": ("screening/exp7_convergence_ablations_other.csv", build_exp7_convergence_ablations),
}

def saved_jobs(relpath, builder):
    commands = {cmd.split()[0].split("=")[-1]: cmd for cmd in builder()}
    with (ROOT/"data"/relpath).open() as f:
        for row in csv.DictReader(f):
            # Later force_exact=1, when part of a recipe, overrides this default.
            yield "legacy_estimator=1 force_exact=0 " + commands[row["tag"]]

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("groups", nargs="+", choices=[*ARCHIVE, "scd"])
    ap.add_argument("--list", action="store_true", help="print the commands instead of executing CD")
    args = ap.parse_args()
    if not args.list:
        Path(DATA).mkdir(exist_ok=True)
    for g in args.groups:
        if g == "scd":
            if not args.list:
                run_scd_checks()
            continue
        relpath, build = ARCHIVE[g]
        jobs = list(saved_jobs(relpath, build))
        if args.list:
            print("\n".join(jobs))
            continue
        dest = Path(DATA)/relpath
        dest.parent.mkdir(exist_ok=True)
        with dest.open("w") as f:
            subprocess.run([BIN, "--batch"], input="\n".join(jobs)+"\n",
                           text=True, stdout=f, check=True)
